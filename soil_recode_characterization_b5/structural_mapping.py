from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from pathlib import Path
R=Path('../soil_recode_reannotation_b3'); B=Path('../soil_recode_external_b4')
read=lambda x:str(next(SeqIO.parse(x,'fasta')).seq)
long=read(R/'GH172_focal.faa');short=read(B/'GH172_glimmer.faa');g151=read('../soil_recode_taxonomy_b2/GH151_candidate.faa')
assert long[51:]==short[1:]
refs={r.id:str(r.seq) for p in [R/'GH172_characterized_refs.faa',Path('GH151_characterized.faa')] for r in SeqIO.parse(p,'fasta')}
al=Align.PairwiseAligner();al.mode='local';al.substitution_matrix=substitution_matrices.load('BLOSUM62');al.open_gap_score=-11;al.extend_gap_score=-1
def mapping(ref,q):
 a=al.align(ref,q)[0];i,j=a.indices;ok=(i>=0)&(j>=0);mp={int(x+1):int(y+1) for x,y in zip(i[ok],j[ok])}
 return mp,a
catalog=[('BAQ28034.1',270,'acid/base'),('BAQ28034.1',291,'nucleophile'),('EGK01287.1',256,'construct E233 / catalytic Glu'),('EGK01287.1',277,'construct E254 / catalytic Glu'),('CCF76527.1',9,'substrate binding'),('CCF76527.1',154,'nucleophile'),('CCF76527.1',235,'acid/base'),('CCF76527.1',503,'active-site complementation')]
rows=[]
for ref,pos,role in catalog:
 for qname,q in ([('GH151',g151)] if ref=='CCF76527.1' else [('GH172_long',long),('GH172_short',short)]):
  mp,a=mapping(refs[ref],q);j=mp.get(pos)
  rows.append([ref,pos,refs[ref][pos-1],role,qname,j,q[j-1] if j else '-',bool(j and refs[ref][pos-1]==q[j-1])])
  Path(f'{qname}_{ref}_pairwise.txt').write_text(str(a))
pd.DataFrame(rows,columns=['ref','ref_pos','ref_aa','role','candidate','candidate_pos','candidate_aa','identical']).to_csv('catalytic_residue_mapping.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False,header=False),flush=True)
contacts=[];interfaces=[];summ=[]
for pdb,ref,qname,q,ligand in [('7V1W','BAQ28034.1','GH172_long',long,'BXX'),('7V1X','BAQ28034.1','GH172_long',long,'FRU'),('8AH3','EGK01287.1','GH172_long',long,''),('8IC8','GLC86735.1','GH172_long',long,''),('6TVK','CCF76527.1','GH151',g151,'')]:
 d=MMCIF2Dict(pdb+'.cif');s=d['_entity_poly.pdbx_seq_one_letter_code_can'][0].replace('\n','').replace(' ','')
 tm,ar=mapping(s,refs[ref]);rq,aq=mapping(refs[ref],q);tq={k:rq[v] for k,v in tm.items() if v in rq}
 res=[]
 for i,(a,b,c) in enumerate(zip(d['_atom_site.Cartn_x'],d['_atom_site.Cartn_y'],d['_atom_site.Cartn_z'])):
  if d['_atom_site.type_symbol'][i] in ('H','D') or d['_atom_site.pdbx_PDB_model_num'][i]!='1':continue
  ls=d['_atom_site.label_seq_id'][i]
  res.append((d['_atom_site.group_PDB'][i],d['_atom_site.label_comp_id'][i],d['_atom_site.auth_asym_id'][i],d['_atom_site.auth_seq_id'][i],int(ls) if ls not in ['.','?'] else -1,(float(a),float(b),float(c))))
 first=d['_entity_poly.pdbx_strand_id'][0].split(',')[0]
 at=[x for x in res if x[4]>0]
 if ligand:
  la=[x for x in res if x[1]==ligand and x[2]==first]
  tree=cKDTree([r[-1] for r in la]);dist,ii=tree.query([r[-1] for r in at]);near={}
  for r,v in zip(at,dist):
   if v<=4.0:
    k=(r[2],r[3],r[4]);near[k]=min(near.get(k,1e9),v)
  for (chain,auth,pos),dist in sorted(near.items()):
   qp=tq.get(pos);rr=tm.get(pos);aa=s[pos-1];short_pos=qp-50 if qp and qp>50 else None
   contacts.append([pdb,ligand,first,chain,auth,pos,aa,rr,qp,q[qp-1] if qp else '-',short_pos,short[short_pos-1] if short_pos else '-',round(dist,3),bool(qp and aa==q[qp-1]),bool(short_pos and aa==short[short_pos-1])])
 if qname=='GH172_long':
  # Structural interfaces within deposited asymmetric unit, not prediction of focal oligomerization.
  ca=[x for x in at if x[2]==first];oa=[x for x in at if x[2]!=first];near={}
  if oa:
   tree=cKDTree([r[-1] for r in oa]);dist,_=tree.query([r[-1] for r in ca])
   for r,v in zip(ca,dist):
    if v<=4.5:near[r[4]]=min(near.get(r[4],1e9),v)
  for pos,v in sorted(near.items()):
   qp=tq.get(pos);interfaces.append([pdb,first,pos,tm.get(pos),s[pos-1],qp,q[qp-1] if qp else '-',bool(qp and qp<=50),round(v,3)])
  lost=[(k,v) for k,v in tq.items() if v<=50]
  print(pdb,'template positions in candidate first 50',len(lost),'observed interface lost',sum(1 for k,v in lost if k in near),flush=True)
 summ.append([pdb,ref,qname,len(s),len(q),len(tq),sum(s[k-1]==q[v-1] for k,v in tq.items())/len(tq),d.get('_refine.ls_d_res_high',[''])[0],d['_struct.title'][0]])
pd.DataFrame(summ,columns=['pdb','reference','candidate','template_length','candidate_length','aligned_positions','identity_aligned_pairs','resolution_A','title']).to_csv('template_mapping_summary.csv',index=False)
pd.DataFrame(contacts,columns=['pdb','ligand','ligand_chain','protein_chain','auth_seq_id','template_pos','template_aa','ref_pos','candidate_long_pos','candidate_long_aa','candidate_short_pos','candidate_short_aa','distance_A','long_identical','short_identical']).to_csv('GH172_ligand_contacts_4A.csv',index=False)
pd.DataFrame(interfaces,columns=['pdb','chain','template_pos','ref_pos','template_aa','candidate_long_pos','candidate_aa','removed_by_short_start','distance_A']).to_csv('GH172_template_interfaces_4p5A.csv',index=False)
print(pd.read_csv('GH172_ligand_contacts_4A.csv').to_string(index=False),flush=True)
