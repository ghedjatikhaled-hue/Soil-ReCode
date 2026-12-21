from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
R=Path(__file__).resolve().parent
F=R/'publication_figures';F.mkdir(exist_ok=True)
d=pd.read_csv(R/'MAG_repertoire_comparison.csv')
s=pd.read_csv(R/'repertoire_scenario_summary.csv')
f=pd.read_csv(R/'pooled_family_comparison.csv')
A='S1_joint_support';B='S2_exact_homology_reconstruction';C='S3_strict_paired_joint_pseudo'
primary=s[s.rule=='nonconflicting'].set_index('scenario')
v1=d[(d.rule=='nonconflicting')&(d.scenario==A)].sort_values('acc')
v2=d[(d.rule=='nonconflicting')&(d.scenario==B)].sort_values('acc')
base='#546776';high='#087F8C';broad='#D39B31';dark='#243D4D';grid='#e7ecee'; red='#AE3D42'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.labelsize':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'ps.fonttype':42,'figure.dpi':120,'savefig.facecolor':'white','axes.linewidth':.8})
def save(fig,n):
    for ext in ['pdf','eps','png']:fig.savefig(F/f'{n}.{ext}',dpi=450 if ext=='png' else 300)
    plt.close(fig)
def title(ax,label):ax.set_title(label,loc='left',fontweight='bold')
def ygrid(ax):ax.set_axisbelow(True);ax.grid(axis='y',color=grid,linewidth=.65)
labels=['Archive','Joint-support','Broad reconstruction'];colors=[base,high,broad]
fig,axs=plt.subplots(2,2,figsize=(6.85,6.35));fig.subplots_adjust(left=.105,right=.97,bottom=.12,top=.95,wspace=.37,hspace=.55)
a=axs[0,0];title(a,'A  Pooled CAZyme-positive loci')
counts=[int(primary.loc[A,'baseline_total']),int(primary.loc[A,'updated_total']),int(primary.loc[B,'updated_total'])]
a.bar(range(3),counts,color=colors,width=.62);ygrid(a);a.set_xticks(range(3),['Archive','Joint\nsupport','Broad'],fontsize=8)
for i,n in enumerate(counts):
    suffix='' if i==0 else f'\n+{100*(n-counts[0])/counts[0]:.1f}%'
    a.text(i,n+75,f'{n:,}{suffix}',ha='center',va='bottom',fontsize=9,fontweight='bold' if i>0 else 'normal')
a.set_ylim(0,max(counts)*1.23);a.set_ylabel('Positive protein loci')
a=axs[0,1];title(a,'B  Net change across 96 MAGs')
z=v2[['acc','net_positive_loci']].merge(v1[['acc','net_positive_loci']],on='acc',suffixes=('_broad','_joint')).sort_values('net_positive_loci_broad')
rank=np.arange(1,len(z)+1)
a.plot(rank,z.net_positive_loci_broad,color=broad,lw=1.7,label='Broad')
a.scatter(rank,z.net_positive_loci_broad,s=11,color=broad)
a.scatter(rank,z.net_positive_loci_joint,s=12,color=high,label='Joint support')
a.set_xlabel('MAGs ranked by broad net gain');a.set_ylabel('Additional positive loci');a.set_xlim(0,97);a.set_ylim(-3,max(z.net_positive_loci_broad)*1.04);a.legend(frameon=False,fontsize=8,loc='upper left')
ygrid(a)
a=axs[1,0];title(a,'C  Positive loci per 1,000 proteins')
dens=[primary.loc[A,'baseline_positive_per_1000'],primary.loc[A,'updated_positive_per_1000'],primary.loc[B,'updated_positive_per_1000']]
a.bar(range(3),dens,color=colors,width=.62);a.set_xticks(range(3),['Archive','Joint\nsupport','Broad'],fontsize=8);a.set_ylabel('Positive loci / 1,000')
for i,n in enumerate(dens):a.text(i,n+.18,f'{n:.2f}',ha='center',va='bottom',fontweight='bold')
a.set_ylim(0,max(dens)*1.23);ygrid(a)
a=axs[1,1];title(a,'D  Family richness per MAG')
series=[v1.baseline_family_richness,v1.updated_family_richness,v2.updated_family_richness]
box=a.boxplot(series,patch_artist=True,showfliers=False,widths=.58,medianprops={'color':'white','linewidth':1.7},whiskerprops={'color':dark},capprops={'color':dark})
for patch,c in zip(box['boxes'],colors):patch.set_facecolor(c);patch.set_edgecolor(c)
rng=np.random.default_rng(4)
for i,ys in enumerate(series,1):
    a.scatter(i+rng.uniform(-.17,.17,len(ys)),ys,color=colors[i-1],s=9,alpha=.45,edgecolors='none')
    a.text(i,max(ys)+1,f'median {np.median(ys):.0f}',ha='center',fontsize=8)
a.set_ylim(0,max(map(max,series))+6);a.set_xticks([1,2,3],['Archive','Joint\nsupport','Broad'],fontsize=8);a.set_ylabel('Distinct families');ygrid(a)
fig.legend(handles=[Patch(color=base,label='Archived proteins'),Patch(color=high,label='Joint-support scenario'),Patch(color=broad,label='Broad reconstruction')],loc='lower center',ncol=3,frameon=False,fontsize=8,bbox_to_anchor=(.5,.005))
save(fig,'Figure_4')
# Supplemental sensitivity and family shifts.
fig,axs=plt.subplots(2,1,figsize=(6.85,6.9),gridspec_kw={'height_ratios':[1.7,2.3]});fig.subplots_adjust(left=.29,right=.95,top=.95,bottom=.09,hspace=.43)
a=axs[0];title(a,'A  Pooled relative gain: sensitivity')
scens=[('nonconflicting',A,'Joint support'),('any_strict',A,'Joint: any strict hit'),('nonconflicting',C,'Strict paired + joint pseudo'),('nonconflicting',B,'Broad'),('nonconflicting','S2_refseq_intersection','Broad: RefSeq intersection'),('any_strict',B,'Broad: any strict hit')]
for i,(rule,scenario,lab) in enumerate(scens):
    row=s[(s.rule==rule)&(s.scenario==scenario)].iloc[0]
    x=row.pooled_pct;y=len(scens)-1-i;c=high if i<3 else broad
    a.errorbar(x,y,xerr=[[x-row.pooled_pct_ci_low],[row.pooled_pct_ci_high-x]],fmt='o',color=c,capsize=3,lw=1.4)
    a.text(row.pooled_pct_ci_high+2,y,f'{x:.1f}%',va='center',fontsize=8)
a.set_yticks(range(6),[x[2] for x in scens][::-1],fontsize=8);a.set_xlim(0,200);a.set_xlabel('Pooled change (%) and 95% MAG-resampling interval');a.xaxis.set_major_locator(MaxNLocator(5));a.set_ylim(-.6,5.6);a.grid(axis='x',color=grid)
a=axs[1];title(a,'B  Largest family-level gains in broad scenario')
z=f[(f.rule=='nonconflicting')&(f.scenario==B)].nlargest(12,'net_occurrences').sort_values('net_occurrences')
y=np.arange(len(z));a.barh(y,z.baseline_locus_family_count,color=base,height=.65,label='Archive')
a.barh(y,z.net_occurrences,left=z.baseline_locus_family_count,color=broad,height=.65,label='Net addition')
for i,(t,g) in enumerate(zip(z.updated_locus_family_count,z.net_occurrences)):
    a.text(t+7,i,f'+{g}',va='center',fontsize=8)
a.set_yticks(y,z.family);a.set_xlim(0,max(z.updated_locus_family_count)*1.18);a.set_xlabel('Locus–family occurrences across 96 MAGs');a.legend(loc='lower right',fontsize=8,frameon=False)
save(fig,'Figure_S6')
