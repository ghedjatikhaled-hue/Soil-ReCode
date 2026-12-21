from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
O=Path(__file__).resolve().parent; R=O.parent; F=O/'figures';F.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'figure.dpi':150})
blue='#137C80';red='#B44842';grey='#D5DDE0';navy='#25445C';gold='#D5A03E'
def save(f,name):
 f.savefig(F/(name+'.pdf'),bbox_inches='tight');f.savefig(F/(name+'.png'),dpi=300,bbox_inches='tight');plt.close(f)
def lab(ax,s):ax.text(-.09,1.06,s,transform=ax.transAxes,fontsize=13,fontweight='bold')
g=pd.read_csv(O/'MAG_level_audit_with_original_metadata.csv')
b=pd.read_csv(O/'MAG_resampling_stability.csv')
c=pd.read_csv(O/'synthetic_control_summary.csv')
# Figure 1: archive signature and paired evidence.
fig,axs=plt.subplots(1,3,figsize=(13,4.2),gridspec_kw={'width_ratios':[1,1.25,1.05]},layout='constrained')
ax=axs[0]; lab(ax,'A')
ax.barh([2,1,0],[96,0,0],color=blue,height=.58)
ax.set_yticks([2,1,0],['Discovery\n96 MAGs','External soil\n119 eligible GCA','Source-matched\n13 eligible GCA'])
for y,t,x in [(2,'96/96',96),(1,'0/119',0),(0,'0/13',0)]:ax.text(x+2,y,t,va='center',fontsize=10,fontweight='bold')
ax.set_xlim(0,114);ax.set_xlabel('Genomes meeting signature');ax.set_title('Coordinate–phase signature',loc='left',fontsize=11)
ax=axs[1];lab(ax,'B')
labels=['External\n(n = 32,383)','RefSeq only\n(n = 32,383)','Strict identity / coverage\n(n = 32,383)']
for i,panel in enumerate(['external','refseq','strict']):
 q=b[b.panel==panel].set_index('endpoint');t=q.loc['phase0_only','numerator'];a=q.loc['archive_only','numerator'];n=32383
 ax.barh(2-i,t/n,color=blue,height=.55)
 ax.barh(2-i,a/n,left=t/n,color=red,height=.55)
 ax.barh(2-i,(n-t-a)/n,left=(t+a)/n,color=grey,height=.55)
 ax.text(t/n/2,2-i,f'{t:,}',ha='center',va='center',color='white',fontweight='bold')
 ax.text((t+a)/n+(n-t-a)/n/2,2-i,f'{n-t-a:,}',ha='center',va='center',color=navy)
 ax.text(.99,2-i-.34,f'archive only: {a}',ha='right',va='top',fontsize=8,color=red)
ax.set_yticks([2,1,0],labels);ax.set_ylim(-.65,2.55);ax.xaxis.set_major_formatter(PercentFormatter(1));ax.set_xlabel('Selected pairs');ax.set_title('Identical-coordinate protein search',loc='left',fontsize=11)
ax=axs[2];lab(ax,'C')
for i,(panel,title) in enumerate([('external_proteomes','All external'),('external_RefSeq_only','RefSeq only')]):
 x=c[(c.panel==panel)&(c.threshold=='standard')].set_index('state').n
 ax.barh(1-i,x['correct_only']/960,color=blue,height=.55)
 ax.barh(1-i,x['neither']/960,left=x['correct_only']/960,color=grey,height=.55)
 ax.text(x['correct_only']/960/2,1-i,str(x['correct_only']),ha='center',va='center',color='white',fontweight='bold')
 ax.text((x['correct_only']+x['neither']/2)/960,1-i,str(x['neither']),ha='center',va='center',color=navy)
 ax.text(.99,1-i-.34,'shift only: 0; both: 0',ha='right',va='top',fontsize=8,color=red)
ax.set_yticks([1,0],['All external','RefSeq only']);ax.set_ylim(-.65,1.55);ax.xaxis.set_major_formatter(PercentFormatter(1));ax.set_xlabel('960 synthetic control pairs');ax.set_title('Frame-perturbation calibration',loc='left',fontsize=11)
fig.legend(handles=[plt.Rectangle((0,0),1,1,color=blue,label='Alternative/correct only'),plt.Rectangle((0,0),1,1,color=red,label='Archived/shifted only'),plt.Rectangle((0,0),1,1,color=grey,label='Neither')],loc='outside lower center',ncol=3,frameon=False)
save(fig,'Figure1_archive_signature_and_pair_controls')
# Figure 2: MAG and taxonomic sensitivity
fig,axs=plt.subplots(1,3,figsize=(13,4.8),gridspec_kw={'width_ratios':[1.1,1,1.1]},layout='constrained')
ax=axs[0];lab(ax,'A');gg=g.sort_values('external_exact_phase0',ascending=False)
ax.scatter(100*gg.genome_gc,gg.external_exact_phase0/gg.pairs,s=14+gg.pairs/15,c=np.where(gg.Phylum=='Actinobacteriota',blue,gold),alpha=.8,edgecolor='white',lw=.3)
ax.axhline(16126/32383,color=navy,linestyle='--',lw=1);ax.set_xlabel('Genome GC (%)');ax.set_ylabel('Exact prediction + alternative-only hit');ax.yaxis.set_major_formatter(PercentFormatter(1));ax.set_title('96 discovery MAGs',loc='left',fontsize=11)
ax.legend(handles=[plt.Line2D([0],[0],marker='o',color='none',markerfacecolor=blue,markeredgecolor='none',label='Actinobacteriota'),plt.Line2D([0],[0],marker='o',color='none',markerfacecolor=gold,markeredgecolor='none',label='Other phyla')],fontsize=8,loc='upper left',frameon=False)
ax=axs[1];lab(ax,'B')
z=b[b.endpoint=='phase0_only_and_exact_Pyrodigal'].set_index('panel').loc[['external','refseq','strict']]
for i,(_,r) in enumerate(z.iterrows()):
 y=2-i
 ax.errorbar(r.ratio,y,xerr=[[r.ratio-r.stability_low],[r.stability_high-r.ratio]],fmt='o',color=blue,capsize=4,lw=2)
 ax.errorbar(r.equal_MAG_mean,y-.18,xerr=[[r.equal_MAG_mean-r.equal_MAG_low],[r.equal_MAG_high-r.equal_MAG_mean]],fmt='s',color=gold,capsize=3,lw=1.6)
 ax.text(r.ratio,y+.14,f'{r.numerator:,}',ha='center',fontsize=9)
ax.set_yticks([1.91,.91,-.09],['External','RefSeq only','Strict hits']);ax.set_ylim(-.5,2.55);ax.set_xlim(0,.65);ax.xaxis.set_major_formatter(PercentFormatter(1));ax.set_xlabel('Fraction of selected pairs');ax.set_title('MAG-resampling stability',loc='left',fontsize=11)
ax.legend(handles=[plt.Line2D([0],[0],marker='o',color=blue,label='Locus-weighted'),plt.Line2D([0],[0],marker='s',color=gold,label='Equal MAG weight')],fontsize=8,loc='lower right',frameon=False)
ax=axs[2];lab(ax,'C');t=pd.read_csv(O/'taxonomy_quality_sensitivity.csv')
z=t[(t.stratum=='Phylum')& (t.MAGs>=3)].sort_values('ratio')
ax.barh(np.arange(len(z)),z.ratio,color=blue,height=.6)
ax.set_yticks(np.arange(len(z)),[f'{r.group} ({r.MAGs})' for _,r in z.iterrows()],fontsize=9)
for i,(_,r) in enumerate(z.iterrows()):ax.text(r.ratio+.02,i,f'{int(r.exact_Pyrodigal_and_phase0_only):,}',va='center',fontsize=8)
ax.axvline(5262/12710,ls='--',color=gold,lw=2,label='Exclude Actinobacteriota')
ax.set_xlim(0,.72);ax.xaxis.set_major_formatter(PercentFormatter(1));ax.set_xlabel('Exact + alternative-only support');ax.set_title('Original published taxonomy',loc='left',fontsize=11);ax.legend(fontsize=8,loc='lower right',frameon=False)
save(fig,'Figure2_genome_cluster_and_taxonomic_robustness')
# Figure 3: independent cohorts, evidence counts not a falsely nested funnel
fig,axs=plt.subplots(1,2,figsize=(12.5,4.9),layout='constrained')
for ax,letter,title,n,vals,labels in [
(axs[0],'A','No original protein ID',2034,[2034,1562,1476,1071,590,516],['V15 nonconflicting loci','External homolog','Same V7 family','Reviewed enzyme homolog','Same CAZy cross-reference','All required layers']),
(axs[1],'B','Paired archived proteins',164,[164,133,130,84,34,34],['V14/V15 + exact prediction','External homolog','Same V7 family','Reviewed enzyme homolog','Same CAZy cross-reference','All required layers'])]:
 lab(ax,letter); y=np.arange(len(labels))[::-1]
 ax.barh(y,np.array(vals)/n,color=[navy]+[blue]*4+[gold],height=.63);ax.set_yticks(y,labels,fontsize=10)
 for yy,v in zip(y,vals):ax.text(v/n+.025,yy,f'{v:,}',va='center',fontsize=10)
 ax.set_xlim(0,1.17);ax.xaxis.set_major_formatter(PercentFormatter(1));ax.set_xlabel('Within each cohort (not necessarily nested)');ax.set_title(title,loc='left',fontsize=12)
save(fig,'Figure3_CAZyme_evidence_separate_cohorts')
