"""Use original published supplemental annotations (not current GTDB)."""
from pathlib import Path
import pandas as pd,numpy as np
O=Path(__file__).resolve().parent;R=O.parent
g=pd.read_csv(O/'MAG_level_audit.csv')
a=pd.read_csv(R/'soil_recode_reannotation_b3/negev_project_phase_audit.csv').query("database=='GenBank'")[['acc','isolate']]
b=pd.read_csv(O/'input_metadata.csv')
a['mag_number']=a.isolate.str.extract(r'(\d+)$').astype(int)
b['mag_number']=b.uploaded_MAG.str.extract(r'(\d+)$').astype(int)
cols=['mag_number','uploaded_MAG','GTDB_Classification','Phylum','Completeness','Contamination','Size\n(Mbp)','% GC']
g=g.merge(a,on='acc',validate='one_to_one').merge(b[cols],on='mag_number',validate='one_to_one')
assert len(g)==96
g['archive_minus_published_nt']=g.genome_nt-(g['Size\n(Mbp)']*1e6).round().astype(int)
g['archive_minus_published_GC_pp']=g.genome_gc*100-g['% GC']
assert (g.archive_minus_published_nt<=0).all()
assert (abs(g.archive_minus_published_nt)/(g['Size\n(Mbp)']*1e6)).max()<.03
assert abs(g.archive_minus_published_GC_pp).max()<1
print('Metadata size agreement',int(g.archive_minus_published_nt.eq(0).sum()),'different',int(g.archive_minus_published_nt.ne(0).sum()),'max difference',int(abs(g.archive_minus_published_nt).max()))
g['numerical_90_5']=np.where((g.Completeness>90)&(g.Contamination<5),'passes_90_5','other')
g['numerical_70_5']=np.where((g.Completeness>=70)&(g.Contamination<=5),'passes_70_5','other')
g.to_csv(O/'MAG_level_audit_with_original_metadata.csv',index=False)
out=[]
def add(stratum,group,x):
 a=x.external_exact_phase0.sum(); n=x.pairs.sum()
 out.append(dict(stratum=stratum,group=group,MAGs=len(x),pairs=n,phase0_only=x.external_phase0_only.sum(),archive_only=x.external_archive_only.sum(),exact_Pyrodigal_and_phase0_only=a,ratio=a/n,RefSeq_exact=x.refseq_exact_phase0.sum(),strict_exact=x.strict_exact_phase0.sum(),pseudo_multilayer=x.pseudo_multilayer.sum(),paired_multilayer=x.paired_multilayer.sum()))
for col in ['Phylum','numerical_90_5','numerical_70_5']:
 for label,x in g.groupby(col):add(col,label,x)
for phylum in sorted(g.Phylum.unique()):add('leave_one_phylum_out',phylum,g[g.Phylum!=phylum])
pd.DataFrame(out).to_csv(O/'taxonomy_quality_sensitivity.csv',index=False)
print(pd.DataFrame(out).to_string(index=False))
