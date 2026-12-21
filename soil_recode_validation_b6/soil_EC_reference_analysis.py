import pandas as pd
v=pd.read_csv('pseudo_multilayer_highest_confidence.csv')
ec={'3.2.1.4':'Endo-beta-1,4-glucanase (cellulase)','3.2.1.8':'Endo-beta-1,4-xylanase','3.2.1.55':'Alpha-L-arabinofuranosidase','3.2.1.37':'Beta-xylosidase','3.2.1.21':'Beta-glucosidase','3.2.1.14':'Chitinase','3.2.1.1':'Alpha-amylase'}
l=[]; details=[]
for k,n in ec.items():
 t=v[v['EC number'].fillna('').apply(lambda x:k in [s.strip() for s in x.split(';')])].copy();t['reference_EC']=k;t['reference_activity_label']=n
 m=t[(t.pident>=50)&(t.qcov>=80)&(t.scov>=80)]
 l.append((k,n,t.locus_id.nunique(),t.acc.nunique(),m.locus_id.nunique(),m.acc.nunique()));details.append(t)
pd.DataFrame(l,columns=['reference_EC','reference_activity_label','candidate_loci','carrier_MAGs','high_identity_50_80_80_loci','high_identity_MAGs']).to_csv('soil_carbohydrate_reference_EC_summary.csv',index=False)
pd.concat(details).to_csv('soil_carbohydrate_reference_EC_loci.csv',index=False)
