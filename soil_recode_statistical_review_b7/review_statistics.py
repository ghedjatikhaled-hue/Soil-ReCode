"""Reconcile all endpoints and quantify MAG-level within-cohort stability."""
from pathlib import Path
import numpy as np,pandas as pd,json
O=Path(__file__).resolve().parent; R=O.parent
B3=R/'soil_recode_reannotation_b3';B4=R/'soil_recode_external_b4';B5=R/'soil_recode_characterization_b5';B6=R/'soil_recode_validation_b6'
def rd(b,n):return pd.read_csv(b/n)
keys=['acc','contig','start','end','strand']
p=rd(B6,'paired_all_32383_Pyrodigal_validation.csv.gz')
q=rd(B6,'all_32383_external_paired_evidence.csv.gz')
assert len(p)==32383 and not p.duplicated(keys).any() and not q.duplicated(keys).any()
p=p.merge(q[keys+['phase','phase0_sha256','export_sha256']],on=keys,validate='one_to_one')
audit=rd(B4,'sequence_phase_summary.csv').query("group=='discovery'").set_index('acc').sort_index()
assert len(audit)==96 and set(p.acc)==set(audit.index)
g=audit[['numeric_CDS','pseudo_nonzero_all','pseudo_nonzero_eligible','pseudo_nonzero_phase0_full_ORF','pseudo_nonzero_phase0_ORF_and_Pyrodigal_exact']].copy()
g['pairs']=p.groupby('acc').size()
for label,col in [('external','external_state'),('refseq','RefSeq_only_state'),('strict','external_high_identity_state')]:
 for state in ['phase0_only','archive_only','neither','both']:
  g[label+'_'+state]=p[col].eq(state).groupby(p.acc).sum().reindex(g.index,fill_value=0)
 g[label+'_exact_phase0']= (p[col].eq('phase0_only') & p.exact_phase0_pyrodigal).groupby(p.acc).sum()
g['pyrodigal_exact']=p.exact_phase0_pyrodigal.groupby(p.acc).sum()
g=g.join(rd(O,'control_sampling_by_MAG.csv').set_index('acc'),validate='one_to_one')
assert g.pairs.sum()==32383 and g.external_phase0_only.sum()==17535 and g.external_archive_only.sum()==7
assert g.external_exact_phase0.sum()==16126 and g.refseq_exact_phase0.sum()==14245 and g.strict_exact_phase0.sum()==8323
assert g.numeric_CDS.sum()==382008 and g.pseudo_nonzero_all.sum()==211445
# Functional groups are separate. Pseudo rows may carry >1 family.
m=rd(B6,'164_multilayer_validation.csv');r=rd(B6,'2034_multilayer_validation.csv.gz')
assert len(m)==164 and r.locus_id.nunique()==2034 and len(r)==2040
r0=r.groupby(['acc','locus_id']).agg(support=('all_support','any'),same_family_V7=('same_family_V7','any'),family_concordance=('CAZy_xref_same_family_row','any'),external=('external_sseqid',lambda x:x.notna().any()),swissprot=('swissprot_sseqid',lambda x:x.notna().any())).reset_index()
assert r0.support.sum()==516 and m.all_support.sum()==34
g['pseudo_CAZyme_loci']=r0.groupby('acc').size()
g['pseudo_multilayer']=r0.groupby('acc').support.sum()
g['paired_CAZyme_crossrelease_exact']=m.groupby('acc').size()
g['paired_multilayer']=m.groupby('acc').all_support.sum()
g=g.fillna(0)
assert g.pseudo_multilayer.sum()==516 and g.paired_multilayer.sum()==34
g['GC_quartile']=pd.qcut(g.genome_gc,4,labels=['Q1','Q2','Q3','Q4'])
g.to_csv(O/'MAG_level_audit.csv')
rng=np.random.default_rng(20261221);idx=rng.integers(0,len(g),size=(20000,len(g)))
n=g.pairs.to_numpy(); den=n[idx].sum(axis=1)
rows=[]
for label in ['external','refseq','strict']:
 for endpoint,a in [('phase0_only',g[label+'_phase0_only'].to_numpy()),('archive_only',g[label+'_archive_only'].to_numpy()),('phase0_minus_archive',(g[label+'_phase0_only']-g[label+'_archive_only']).to_numpy()),('phase0_only_and_exact_Pyrodigal',g[label+'_exact_phase0'].to_numpy())]:
  v=a.sum()/n.sum();boot=a[idx].sum(axis=1)/den
  mag_rate=a/n; boot_equal=mag_rate[idx].mean(axis=1)
  loo=(a.sum()-a)/(n.sum()-n)
  # omit three MAGs with largest counts for endpoint; ties by acc
  top=np.argsort(-a,kind='stable')[:3]; keep=np.ones(len(n),bool);keep[top]=False
  rows.append(dict(panel=label,endpoint=endpoint,numerator=int(a.sum()),denominator=int(n.sum()),ratio=v,stability_low=np.quantile(boot,.025),stability_high=np.quantile(boot,.975),equal_MAG_mean=mag_rate.mean(),equal_MAG_low=np.quantile(boot_equal,.025),equal_MAG_high=np.quantile(boot_equal,.975),leave_one_MAG_out_min=loo.min(),leave_one_MAG_out_max=loo.max(),omit_three_largest_rate=a[keep].sum()/n[keep].sum(),positive_MAGs=int((a>0).sum()),zero_MAGs=int((a==0).sum()),negative_MAGs=int((a<0).sum())))
pd.DataFrame(rows).to_csv(O/'MAG_resampling_stability.csv',index=False)
cols=['pairs','external_phase0_only','external_archive_only','external_exact_phase0','refseq_exact_phase0','strict_exact_phase0']
quart=g.groupby('GC_quartile',observed=True).agg(MAGs=('pairs','size'),GC_min=('genome_gc','min'),GC_max=('genome_gc','max'),**{c:(c,'sum') for c in cols})
for c in cols[1:]:quart[c+'_rate']=quart[c]/quart.pairs
quart.to_csv(O/'GC_quartile_sensitivity.csv')
# Frame offset & strand sensitivity, both based on same loci
p['length_nt']=p.end-p.start+1
p['length_quartile']=pd.qcut(p.length_nt,4,duplicates='drop')
out=[]
for col in ['phase','strand','length_quartile']:
 for level,x in p.groupby(col,observed=True):
  out.append(dict(stratum=col,level=str(level),pairs=len(x),MAGs=x.acc.nunique(),external_phase0_only=sum(x.external_state=='phase0_only'),external_archive_only=sum(x.external_state=='archive_only'),external_exact_phase0=sum((x.external_state=='phase0_only')&x.exact_phase0_pyrodigal),refseq_exact_phase0=sum((x.RefSeq_only_state=='phase0_only')&x.exact_phase0_pyrodigal)))
pd.DataFrame(out).to_csv(O/'paired_stratum_sensitivity.csv',index=False)
# Control assay: coordinate coverage recheck, identical settings, both sequence labels.
c=rd(O,'synthetic_control_pairs.csv');assert len(c)==960 and c.acc.nunique()==96
summary=[]
for db in ['external_proteomes','external_RefSeq_only']:
 hits=pd.read_csv(O/f'control_{db}.tsv',sep='\t',header=None,names=['qseqid','sseqid','pident','length','qlen','slen','qstart','qend','sstart','send','evalue','bitscore'])
 hits['qcov']=(hits.qend-hits.qstart+1)/hits.qlen;hits['scov']=(hits.send-hits.sstart+1)/hits.slen
 for threshold,id0,cov in [('standard',30,.7),('strict',50,.8)]:
  passing=set(hits[(hits.pident>=id0)&(hits.qcov>=cov)&(hits.scov>=cov)&(hits.evalue<=1e-10)].qseqid)
  t=c.pair_id.add('_true').isin(passing);s=c.pair_id.add('_shift').isin(passing)
  states=np.select([t&~s,~t&s,t&s],['correct_only','shift_only','both'],default='neither')
  c[db+'_'+threshold]=states
  for name in ['correct_only','shift_only','both','neither']:
   summary.append(dict(panel=db,threshold=threshold,state=name,n=int((states==name).sum()),denominator=len(states),MAGs=c.loc[states==name,'acc'].nunique()))
c.to_csv(O/'synthetic_control_outcomes.csv',index=False)
pd.DataFrame(summary).to_csv(O/'synthetic_control_summary.csv',index=False)
print('MAG-level endpoints:',g[cols].sum().to_dict());print(pd.DataFrame(rows).query("panel=='external'").to_string(index=False));print(quart.to_string());print(pd.DataFrame(summary).to_string(index=False))
