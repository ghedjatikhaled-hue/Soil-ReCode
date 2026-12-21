import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
def save(f,n):
 f.savefig(n+'.pdf',bbox_inches='tight');f.savefig(n+'.png',bbox_inches='tight',dpi=230);plt.close(f)
g=pd.read_csv('paired_all_32383_Pyrodigal_validation.csv.gz')
fig,ax=plt.subplots(1,2,figsize=(12,4.9),gridspec_kw={'width_ratios':[1.2,1]})
a=ax[0];vals=[17535,16126,14245,8323,7];labs=['Alternative only: pooled panel','Pooled + exact gene call','RefSeq only + exact gene call','Stricter similarity + exact gene call','Archive only: pooled panel']
a.barh(range(5),vals,color=['#4789a0','#137d75','#137d75','#137d75','#b75642'],height=.64)
for i,v in enumerate(vals):a.text(v+250,i,f'{v:,}',va='center',fontweight='bold')
a.invert_yaxis();a.set_yticks(range(5),labs);a.set_xlim(0,19800);a.set_xlabel('Genomic loci');a.set_title('A  Matched-coordinate evidence',loc='left',fontweight='bold');a.grid(axis='x',alpha=.18)
a=ax[1];t=g[g.exact_phase0_pyrodigal & g.external_state.eq('phase0_only')].groupby('acc').size();t=t.sort_values(ascending=False)
a.bar(range(1,len(t)+1),t,color='#137d75',width=.88);a.set_title('B  Distribution across 91 carrier MAGs',loc='left',fontweight='bold');a.set_xlabel('MAGs ranked by number of concordant loci');a.set_ylabel('Concordant loci');a.grid(axis='y',alpha=.18)
fig.suptitle('Independent protein similarity supports alternative coding frames',fontsize=14,fontweight='bold')
fig.text(.5,.01,'32,383 eligible pairs; DIAMOND E ≤ 10⁻¹⁰, identity ≥30%, bidirectional coverage ≥70%; stricter: 50%, 80%, 80%.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.05,1,.91));save(fig,'Figure8_external_homology_validation')
fig,ax=plt.subplots(1,2,figsize=(11.8,5.0))
labels=['External homolog','Reviewed Swiss-Prot homolog','Same CAZy family cross-reference','Historical V7 same family','All additional evidence']
for a,n,vals,title in zip(ax,[164,2034],[[133,84,34,130,34],[1562,1071,590,1476,516]],['A  Matched translated-protein loci','B  Pseudo-CDS candidate loci']):
 y=np.arange(len(vals));a.barh(y,np.array(vals)*100/n,color=['#5193ae','#5193ae','#856da5','#a28a59','#137d75'],height=.6)
 for i,v in enumerate(vals):a.text(v*100/n+2,i,f'{v:,}/{n:,}',fontweight='bold',va='center',fontsize=9)
 a.invert_yaxis();a.set_yticks(y,labels if a is ax[0] else ['']*len(labels));a.set_xlim(0,112);a.set_xlabel('Fraction of tested loci (%)');a.set_title(title,loc='left',fontweight='bold');a.grid(axis='x',alpha=.15)
fig.suptitle('Complementary functional evidence in two non-overlapping cohorts',fontweight='bold',fontsize=13)
fig.text(.5,.02,'Categories overlap and are not sequential. Reviewed annotations and family matches do not demonstrate catalytic activity.',ha='center',fontsize=9)
fig.tight_layout(rect=(0,.06,1,.92));save(fig,'Figure9_multilayer_functional_evidence')
t=pd.read_csv('soil_carbohydrate_reference_EC_summary.csv')
fig,a=plt.subplots(figsize=(9.5,4.5));y=np.arange(len(t));a.barh(y,t.candidate_loci,color='#6ba6a0',height=.57,label='Loci with corresponding reference EC')
a.barh(y,t.high_identity_50_80_80_loci,color='#18796e',height=.57,label='Also strict identity/coverage')
for i,v in enumerate(t.candidate_loci):a.text(v+.5,i,str(v),va='center',fontweight='bold')
a.set_yticks(y,t.reference_activity_label);a.invert_yaxis();a.set_xlim(0,42);a.set_xlabel('Candidate loci (non-exclusive EC categories)')
a.set_title('Reference activities among 516 multilayer-supported candidate loci',fontweight='bold',loc='left');a.grid(axis='x',alpha=.15);fig.legend(loc='upper center',bbox_to_anchor=(.64,.91),frameon=False,fontsize=8,ncol=2)
fig.text(.5,.015,'EC labels refer to homologs, not demonstrated activities in the recovered proteins. Stricter: ≥50% identity and ≥80% both coverages.',ha='center',fontsize=8)
fig.tight_layout(rect=(0,.05,1,.83));save(fig,'Figure10_soil_carbohydrate_reference_activities')
