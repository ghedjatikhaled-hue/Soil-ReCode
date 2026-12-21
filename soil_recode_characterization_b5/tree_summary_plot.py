from Bio import Phylo
import pandas as pd
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import json
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42})
summ=[]
for prefix,family,focal in [('GH172_ML','GH172','AVDCRST_MAG58-2117'),('GH151_ML','GH151','AVDCRST_MAG58-2106'),('GH151_full_ML','GH151','AVDCRST_MAG58-2106')]:
 t=Phylo.read(prefix+'.treefile','newick')
 panel=pd.read_csv(f'{family}_tree_panel.csv').set_index('id')
 ends=t.get_terminals();target=next(x for x in ends if x.name==focal)
 near=sorted([(t.distance(target,x),x.name,panel.loc[x.name,'source']) for x in ends if x!=target])
 nearref=sorted(x for x in near if x[2]=='characterized')
 # Unrooted tree edge support around immediate clade in IQ-TREE representation; no ancestral direction.
 pa=t.get_path(target)[-2];siblings=[x.name for x in pa.get_terminals() if x!=target]
 summary=dict(tree=prefix,tips=len(ends),focal=focal,immediate_split_support=pa.name,immediate_clade_other_tips=siblings,nearest_tips=near[:6],nearest_characterized=nearref[:3])
 # Find largest focal-containing unrooted split excluding the characterized tips.
 allnames={x.name for x in ends}; char=set(panel.index[panel.source=='characterized']); splits=[]
 for c in t.get_nonterminals():
  if c.name and '/' in c.name:
   ns={x.name for x in c.get_terminals()}; ns=ns if focal in ns else allnames-ns
   if focal in ns and not ns&char:splits.append((len(ns),c.name,sorted(ns)))
 if splits:
  count,support,tips=max(splits,key=lambda x:x[0]);summary['largest_focal_split_excluding_characterized']={'tips':count,'SH_aLRT_UFBoot':support,'members':tips,'recovered_loci':sum(panel.loc[x,'source']=='recovered' for x in tips)}
 print(summary,flush=True);summ.append(summary)
 # midpoint for display only; unrooted supports preserved; label candidate + reference classes.
 t.root_at_midpoint();t.ladderize()
 fig,ax=plt.subplots(figsize=(10, max(5.3,.24*len(ends)+1.5)))
 def lab(c):return c.name if c.is_terminal() else None
 def color(name):
  if name==focal:return '#b12837'
  src=panel.loc[name,'source']
  return '#0b7b69' if src=='recovered' else '#2259a4' if src=='characterized' else '#555555'
 def bl(c):
  if c.is_terminal() or not c.name or '/' not in c.name or (c.branch_length or 0)<.12:return None
  try:
   s,u=map(float,c.name.split('/'))
   return c.name if s>=80 and u>=95 else None
  except ValueError:return None
 Phylo.draw(t,axes=ax,do_show=False,label_func=lab,label_colors=color,branch_labels=bl,show_confidence=False)
 ax.set_ylabel('');ax.set_xlabel('Substitutions/site (LG+Γ4)');ax.set_yticks([]);ax.set_title(f'{prefix.replace("_"," ")} | {len(ends)} sequences',loc='left',fontweight='bold')
 ax.text(0,-.04,'Red: focal candidate  •  Green: recovered loci  •  Blue: characterized references  •  Gray: nr neighbors\nMidpoint display only; selected labels SH-aLRT/UFBoot ≥ 80/95 on longer branches. Targeted panel, not exhaustive family sampling.',transform=ax.transAxes,fontsize=8,va='top')
 for side in ['top','right','left']:ax.spines[side].set_visible(False)
 fig.tight_layout();fig.savefig(prefix+'_tree.pdf',bbox_inches='tight');fig.savefig(prefix+'_tree.png',bbox_inches='tight',dpi=160);plt.close(fig)
Path('phylogeny_summary.json').write_text(json.dumps(summ,indent=2))
