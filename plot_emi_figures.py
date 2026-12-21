"""Standalone publication-size remake of figures from frozen analysis tables.
Scientific plot rendering only; no generative image models.
Requires numpy, pandas, matplotlib and Biopython.
"""
from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from Bio import Phylo
R=Path(__file__).resolve().parent
B7=R/'soil_recode_statistical_review_b7'
B5=R/'soil_recode_characterization_b5'
F=R/'publication_figures';F.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'figure.dpi':120,'savefig.facecolor':'white','axes.linewidth':.8})
blue='#087F8C';red='#AE3D42';grey='#DCE3E6';navy='#25445C';gold='#D39B31'
def save(fig,name):
    for ext in ['pdf','eps','png']:
        fig.savefig(F/(name+'.'+ext),dpi=450 if ext=='png' else 300)
    plt.close(fig)
def title(ax,label):
    ax.set_title(label,loc='left',fontweight='bold')
def frac(ax):
    ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0));ax.set_xlim(0,1)
    ax.grid(axis='x',color='#eeeeee',linewidth=.65);ax.set_axisbelow(True)
def countbar(ax,y,a,b,n):
    x=a/n;z=b/n
    ax.barh(y,x,height=.52,color=blue)
    ax.barh(y,z,left=x,height=.52,color=red)
    ax.barh(y,1-x-z,left=x+z,height=.52,color=grey)
    ax.text(x/2,y,f'{a:,}',ha='center',va='center',color='white',fontweight='bold',fontsize=9)
    ax.text(x+z+(1-x-z)/2,y,f'{n-a-b:,}',ha='center',va='center',color=navy,fontsize=9)
    if b:ax.text(.995,y-.36,f'archive only: {b}',ha='right',va='top',fontsize=8,color=red)
    return x
b=pd.read_csv(B7/'MAG_resampling_stability.csv')
g=pd.read_csv(B7/'MAG_level_audit_with_original_metadata.csv')
ctl=pd.read_csv(B7/'synthetic_control_summary.csv')
fig,axs=plt.subplots(3,1,figsize=(6.65,7.9),gridspec_kw={'height_ratios':[1.6,2.2,1.75]})
fig.subplots_adjust(left=.24,right=.95,top=.96,bottom=.10,hspace=.68)
a=axs[0];title(a,'A   Coordinate–phase signature')
a.barh([2,1,0],[96,0,0],color=blue,height=.5);a.set_yticks([2,1,0],['Discovery\n(96 MAGs)','External\n(119 eligible)','Source-matched\n(13 eligible)'])
for y,v,lab in [(2,96,'96/96'),(1,0,'0/119'),(0,0,'0/13')]:a.text(v+2,y,lab,va='center',fontweight='bold')
a.set_xlim(0,112);a.set_xlabel('Assemblies meeting signature')
a=axs[1];title(a,'B   Homology outcomes at identical intervals')
for i,pan in enumerate(['external','refseq','strict']):
    q=b[b.panel==pan].set_index('endpoint')
    countbar(a,2-i,int(q.loc['phase0_only','numerator']),int(q.loc['archive_only','numerator']),32383)
a.set_yticks([2,1,0],['50 proteomes','RefSeq only','Strict filter']);a.set_ylim(-.6,2.55);frac(a);a.set_xlabel('32,383 selected pairs per search')
a=axs[2];title(a,'C   Synthetic frame controls')
for i,pan in enumerate(['external_proteomes','external_RefSeq_only']):
    q=ctl[(ctl.panel==pan)&(ctl.threshold=='standard')].set_index('state')
    countbar(a,1-i,int(q.loc['correct_only','n']),0,960)
a.text(.995,-.46,'Shifted only = 0; both = 0 (both searches)',ha='right',va='top',fontsize=8,color=red)
a.set_yticks([1,0],['50 proteomes','RefSeq only']);a.set_ylim(-.75,1.5);frac(a);a.set_xlabel('960 synthetic pairs per search')
fig.legend(handles=[Patch(color=blue,label='Alternative / correct only'),Patch(color=red,label='Archive / shifted only'),Patch(color=grey,label='Neither')],loc='lower center',ncol=3,frameon=False,fontsize=8,bbox_to_anchor=(.5,.008))
save(fig,'Figure_1')
# Figure 2. Scatter plus interval panels across full page width.
fig=plt.figure(figsize=(6.65,7.6));gs=fig.add_gridspec(3,1,height_ratios=[2.25,1.7,2.2]);axs=[fig.add_subplot(gs[i]) for i in range(3)]
fig.subplots_adjust(left=.25,right=.97,top=.96,bottom=.07,hspace=.67)
a=axs[0];title(a,'A   Genome-level support versus GC content')
for label,color,subset in [('Actinobacteriota',blue,g[g.Phylum=='Actinobacteriota']),('Other phyla',gold,g[g.Phylum!='Actinobacteriota'])]:
    a.scatter(100*subset.genome_gc,subset.external_exact_phase0/subset.pairs,s=14+subset.pairs/15,color=color,edgecolor='white',linewidth=.35,label=label)
a.axhline(16126/32383,linestyle='--',color=navy,label='_nolegend_');a.set_xlabel('Genome GC (%)');a.set_ylabel('Exact + alternative-only');a.yaxis.set_major_formatter(PercentFormatter(1,decimals=0));a.legend(frameon=False,fontsize=8,loc='upper left')
a=axs[1];title(a,'B   Within-cohort MAG resampling')
z=b[b.endpoint=='phase0_only_and_exact_Pyrodigal'].set_index('panel').loc[['external','refseq','strict']]
for i,(_,r) in enumerate(z.iterrows()):
    y=2-i
    a.errorbar(r.ratio,y,xerr=[[r.ratio-r.stability_low],[r.stability_high-r.ratio]],fmt='o',color=blue,capsize=3,lw=1.7)
    a.errorbar(r.equal_MAG_mean,y-.19,xerr=[[r.equal_MAG_mean-r.equal_MAG_low],[r.equal_MAG_high-r.equal_MAG_mean]],fmt='s',color=gold,capsize=3,lw=1.5)
    a.text(r.ratio+.045,y,f'{r.numerator:,}',va='center',fontsize=8)
a.set_yticks([1.91,.91,-.09],['50 proteomes','RefSeq only','Strict filter'])
a.set_ylim(-.5,2.45);a.set_xlim(0,.65);a.xaxis.set_major_formatter(PercentFormatter(1,decimals=0));a.set_xlabel('Fraction of selected pairs')
a.legend(handles=[Line2D([0],[0],marker='o',color=blue,label='Locus-weighted'),Line2D([0],[0],marker='s',color=gold,label='Equal MAG weight')],loc='lower right',fontsize=8,frameon=False)
a=axs[2];title(a,'C   Sensitivity by original published phylum')
t=pd.read_csv(B7/'taxonomy_quality_sensitivity.csv');z=t[(t.stratum=='Phylum')&(t.MAGs>=3)].sort_values('ratio')
y=np.arange(len(z));a.barh(y,z.ratio,color=blue,height=.62)
a.set_yticks(y,[f'{r.group} ({r.MAGs})' for _,r in z.iterrows()],fontsize=8)
for i,(_,r) in enumerate(z.iterrows()):a.text(r.ratio+.013,i,f'{int(r.exact_Pyrodigal_and_phase0_only):,}',va='center',fontsize=8)
a.axvline(5262/12710,linestyle='--',color=gold,label='Excluding Actinobacteriota');a.set_xlim(0,.72);a.xaxis.set_major_formatter(PercentFormatter(1,decimals=0));a.set_xlabel('Exact prediction + alternative-only hit');a.legend(loc='lower right',fontsize=7.5,frameon=False)
save(fig,'Figure_2')
# Distinct sets of candidate endpoints.
fig,axs=plt.subplots(2,1,figsize=(6.65,6.2));fig.subplots_adjust(left=.36,right=.96,top=.95,bottom=.085,hspace=.54)
for ax,n,counts,lab,sub in [
 (axs[0],2034,[2034,1562,1476,1071,590,516],['Initial nonconflicting V15','External homolog','Same historical V7 family','Reviewed enzyme homolog','Matching CAZy reference','Joint support'],'A   Pseudo-CDS without archived protein ID'),
 (axs[1],164,[164,133,130,84,34,34],['Shared V14/V15 + exact','External homolog','Same historical V7 family','Reviewed enzyme homolog','Matching CAZy reference','Joint support'],'B   Actual archived protein / alternative pairs')]:
    yy=np.arange(6)[::-1];ax.barh(yy,np.array(counts)/n,color=[navy]+[blue]*4+[gold],height=.64)
    ax.set_yticks(yy,lab,fontsize=8.5)
    for y,v in zip(yy,counts):ax.text(v/n+.025,y,f'{v:,}',va='center',fontsize=9,fontweight='bold' if v==counts[-1] and y==0 else 'normal')
    ax.set_xlim(0,1.17);ax.xaxis.set_major_formatter(PercentFormatter(1,decimals=0));ax.set_xlabel('Fraction of starting cohort');title(ax,sub)
save(fig,'Figure_3')
# Supporting figures; exact raw trees, preserving topology and midpoint display.
for prefix,family,focal,out,subtitle in [('GH172_ML','GH172','AVDCRST_MAG58-2117','Figure_S3','GH172 domain tree'),('GH151_ML','GH151','AVDCRST_MAG58-2106','Figure_S4','GH151 domain tree'),('GH151_full_ML','GH151','AVDCRST_MAG58-2106','Figure_S5','GH151 full-length tree')]:
    tree=Phylo.read(B5/(prefix+'.treefile'),'newick');panel=pd.read_csv(B5/(family+'_tree_panel.csv')).set_index('id')
    n=len(tree.get_terminals());tree.root_at_midpoint();tree.ladderize()
    fig,a=plt.subplots(figsize=(6.65, max(4.6,.115*n+1.4)))
    fig.subplots_adjust(left=.045,right=.84,top=.94,bottom=.085 if n>30 else .16)
    def lab(c):return c.name if c.is_terminal() else None
    def col(name):
        if name==focal:return red
        src=panel.loc[name,'source']
        return '#0B7B69' if src=='recovered' else '#2259A4' if src=='characterized' else '#555555'
    def bl(c):
        if c.is_terminal() or not c.name or '/' not in c.name or (c.branch_length or 0)<(.36 if n>30 else .12):return None
        try:
            s,u=map(float,c.name.split('/'))
            return c.name if s>=80 and u>=95 else None
        except ValueError:return None
    with plt.rc_context({'font.size':7.5 if n>30 else 8.5,'axes.labelsize':9,'xtick.labelsize':8,'axes.linewidth':.75,'lines.linewidth':.85}):
        Phylo.draw(tree,axes=a,do_show=False,label_func=lab,label_colors=col,branch_labels=bl,show_confidence=False)
    a.set_ylabel('');a.set_xlabel('Substitutions/site (LG+Γ4)');a.set_yticks([])
    a.set_title(f'{subtitle} ({n} sequences)',loc='left',fontweight='bold')
    for side in ['top','right','left']:a.spines[side].set_visible(False)
    fig.legend(handles=[Line2D([0],[0],color=red,label='Focal'),Line2D([0],[0],color='#0B7B69',label='Recovered'),Line2D([0],[0],color='#2259A4',label='Characterized'),Line2D([0],[0],color='#555555',label='Other homologs')],loc='lower center',ncol=4,fontsize=7.5,frameon=False,bbox_to_anchor=(.5,.01))
    save(fig,out)
