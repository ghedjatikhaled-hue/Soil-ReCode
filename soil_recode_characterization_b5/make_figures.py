import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
from Bio import Phylo
from pathlib import Path
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
def save(fig,name):
 fig.savefig(name+'.pdf',bbox_inches='tight',dpi=300);fig.savefig(name+'.png',bbox_inches='tight',dpi=220);plt.close(fig)
# Figure: exact paired results, distinct conservative intersection.
fig,ax=plt.subplots(1,2,figsize=(12.2,4.6),gridspec_kw={'width_ratios':[1.05,1]})
a=ax[0];labels=['V14 phase-0 only','V15 phase-0 only','Shared family (V14 & V15)','Shared + exact Pyrodigal','Archived protein (either)'];vals=[194,191,175,164,0]
y=np.arange(len(vals));a.barh(y,vals,color=['#7396b3','#7396b3','#2b857c','#166c5a','#a6a8ab'],height=.58)
for yy,val in zip(y,vals):a.text(val+3,yy,str(val),va='center',fontweight='bold')
a.set_yticks(y,labels);a.invert_yaxis();a.set_xlim(0,215);a.set_xlabel('Matched genomic loci');a.set_title('A  CAZyme domain signal',loc='left',fontweight='bold');a.grid(axis='x',alpha=.2)
a=ax[1];x=pd.read_csv('paired_consensus_V14_V15_pyrodigal.csv');x=x[x.pyrodigal_exact]
g=x.groupby('acc').size().sort_values(ascending=False)
a.bar(range(1,len(g)+1),g,color='#166c5a',width=.8);a.set_xlabel('48 MAGs, ordered by recovered loci');a.set_ylabel('Concordant loci');a.set_title('B  Distribution across carrier MAGs',loc='left',fontweight='bold');a.grid(axis='y',alpha=.2)
fig.suptitle('Functional repercussion of alternative translation at 32,383 archived loci',fontweight='bold',fontsize=13);fig.text(.5,.015,'dbCAN full and independent-domain E ≤ 10⁻¹⁵; profile coverage ≥70%. Same DNA coordinates; not enzyme activity.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.06,1,.92));save(fig,'Figure6_paired_functional_recovery')
# Candidate comparison. Coordinates are sequence maps not structure predictions.
fig,ax=plt.subplots(2,1,figsize=(10,5.6),gridspec_kw={'height_ratios':[1.15,1]})
a=ax[0]
a.barh(1,360,left=0,height=.27,color='#bad3d0');a.barh(0,310,left=50,height=.27,color='#bad3d0');a.barh(1,50,left=0,height=.27,color='#d4a754')
for pos,lab in [(245,'E245'),(267,'E267')]:
 a.plot([pos,pos],[.85,1.15],color='#a52d35',lw=3);a.annotate(lab,(pos,1.15),(pos,1.43),ha='center',fontsize=9,arrowprops={'arrowstyle':'-','color':'#a52d35'},color='#a52d35')
 a.plot([pos,pos],[-.15,.15],color='#a52d35',lw=3);a.annotate(f'E{pos-50}',(pos,-.15),(pos,-.43),ha='center',fontsize=9,color='#a52d35')
a.set_yticks([0,1],['Glimmer 310 aa','Pyrodigal 360 aa']);a.set_xlim(0,365);a.set_ylim(-.65,1.65)
a.set_title('A  GH172 boundary variants preserve both catalytic glutamates',loc='left',fontweight='bold');a.set_xlabel('Long candidate sequence coordinates (aa)');a.text(25,1,'50 aa',ha='center',va='center',fontsize=9);a.grid(axis='x',alpha=.15)
a=ax[1];a.barh(0,678,height=.3,color='#bad3d0');a.barh(0,136,left=30,height=.3,color='#5a8da8');a.text(98,0,'HMM span',ha='center',va='center',color='white',fontsize=8)
for pos,lab,y in [(12,'D12',.45),(165,'D165',.45),(245,'E245',-.46),(521,'H521',.45)]:
 a.plot([pos,pos],[-.16,.16],color='#a52d35',lw=3);a.annotate(lab,(pos,.16 if y>0 else -.16),(pos,y),ha='center',color='#a52d35',arrowprops={'arrowstyle':'-','color':'#a52d35'})
a.set_yticks([0],['GH151 678 aa']);a.set_xlim(0,685);a.set_ylim(-.65,.69);a.set_xlabel('Candidate sequence coordinates (aa)');a.set_title('B  GH151 preserves four literature-supported functional positions',loc='left',fontweight='bold');a.grid(axis='x',alpha=.15)
fig.suptitle('Sequence-to-template mapping (not a target structure prediction)',fontweight='bold',fontsize=13);fig.tight_layout(rect=(0,0,1,.92));save(fig,'Figure7_catalytic_and_boundary_mapping')
