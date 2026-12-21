import pandas as pd,json
from pathlib import Path
from collections import Counter
from Bio import SeqIO
p=pd.read_csv('paired_consensus_V14_V15_pyrodigal.csv');p=p[p.pyrodigal_exact].copy()
p['shared_families']=[';'.join(sorted(set(a.split(';'))&set(b.split(';')))) for a,b in zip(p.phase0_families_v15,p.phase0_families_v14)]
p['single_family_both']=p.phase0_families_v15.eq(p.phase0_families_v14)&~p.phase0_families_v15.str.contains(';')
p.to_csv('paired_high_confidence_164.csv',index=False)
p[p.single_family_both].to_csv('paired_single_family_152.csv',index=False)
s=pd.read_csv('GH172_start_homolog_alignment.csv');s=s[s.near_homolog & s.id.ne('AVDCRST_MAG58-2117')]
c=pd.read_csv('GH172_ligand_contacts_4A.csv')
summary=dict(paired_loci=32383,unique_protein_sequences=64667,archive_either_version=0,phase0_V14=194,phase0_V15=191,shared_family_versions=175,shared_plus_exact_Pyrodigal=len(p),shared_plus_exact_genomes=p.acc.nunique(),shared_plus_exact_families=len(set(';'.join(p.shared_families).split(';'))),single_family_both=int(p.single_family_both.sum()),single_family_both_genomes=p[p.single_family_both].acc.nunique(),single_family_both_families=p[p.single_family_both].phase0_families_v15.nunique(),GH172_near_homologs=len(s),GH172_near_homologs_40_of_first50=int((s.first50_aligned>=40).sum()),GH172_near_homologs_50_of_first50=int((s.first50_aligned==50).sum()),GH172_first50_median_identical=float(s.first50_identical.median()),GH172_ligand_contacts={str(x):dict(total=len(y),identical=int(y.long_identical.sum())) for x,y in c.groupby('pdb')})
Path('batch5_results.json').write_text(json.dumps(summary,indent=2))
print(summary)
