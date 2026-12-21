"""Locus-count reconstruction using the frozen jointly scanned sequence-to-family calls."""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations
import json,math
import pandas as pd,numpy as np
R=Path(__file__).resolve().parent; WS=R.parent
def tf(s):return s.astype(str).str.lower().eq('true')
def pct(a,b):return 100*a/b if b else float('nan')
def family_class(f):return ''.join(x for x in f if x.isalpha())
hits=pd.read_csv(R/'pooled_V15_strict_domain_hits.csv.gz')
assert (hits.full_E<=1e-15).all() and (hits.domain_iE<=1e-15).all() and (hits.profile_coverage>=.7).all()
allhits={};primary={};ambig=set();conflict_rows=[]
for h,f in hits.groupby('protein_sha256',sort=False):
    d=list(f.itertuples());fam=frozenset(f.family)
    allhits[h]=fam;bad=[]
    for a,b in combinations(d,2):
        if a.family==b.family:continue
        overlap=max(0,min(a.target_to,b.target_to)-max(a.target_from,b.target_from)+1)
        if overlap/min(a.target_to-a.target_from+1,b.target_to-b.target_from+1)>=.5:
            bad.append((a.family,b.family,overlap))
    if bad:
        ambig.add(h);conflict_rows.append(dict(protein_sha256=h,families=';'.join(sorted(fam)),num_conflicting_pairs=len(bad),example_conflict=f'{bad[0][0]}:{bad[0][1]}'))
    else:primary[h]=fam
pd.DataFrame(conflict_rows,columns=['protein_sha256','families','num_conflicting_pairs','example_conflict']).to_csv(R/'conflicting_domain_profiles.csv',index=False)
print('Strict profile-positive unique sequences',len(allhits),'nonconflicting',len(primary),'conflicting',len(ambig))
bd=pd.read_csv(R/'archive_protein_inventory.csv.gz',keep_default_na=False)
p=pd.read_csv(R/'paired_replacement_mapping.csv.gz',keep_default_na=False)
u=pd.read_csv(R/'pseudo_addition_mapping.csv.gz',keep_default_na=False)
meta=pd.read_csv(R/'inputs/MAG_level_audit_with_original_metadata.csv')
assert bd.acc.nunique()==p.acc.nunique() or bd.acc.nunique()==96
assert len(bd)==bd[['acc','protein_id']].drop_duplicates().shape[0]
assert len(u)==u.coordinate_id.nunique()
assert meta.acc.nunique()==96
assert len(p)==16126 and len(u)==143356
# Check consistency and enumerate methods.
scenarios={
 'S1_joint_support':(tf(p.replacement_eligible)&tf(p.joint_prior_support),tf(u.addition_eligible)&tf(u.joint_prior_support)),
 'S2_exact_homology_reconstruction':(tf(p.replacement_eligible),tf(u.addition_eligible)),
 'S3_strict_paired_joint_pseudo':(tf(p.replacement_eligible)&tf(p.stricter_similarity_exact),tf(u.addition_eligible)&tf(u.joint_prior_support)),
 'S2_exclude_opposite_overlap':(tf(p.replacement_eligible),tf(u.addition_eligible)&~tf(u.opposite_strand_overlap_ge50)),
 'S2_refseq_intersection':(tf(p.replacement_eligible)&tf(p.refseq_only_exact),tf(u.addition_eligible)),
 'S1_exclude_opposite_overlap':(tf(p.replacement_eligible)&tf(p.joint_prior_support),tf(u.addition_eligible)&tf(u.joint_prior_support)&~tf(u.opposite_strand_overlap_ge50))
}
F=frozenset()
rows=[];family_rows=[];event_rows=[]
# Mark all selected events once for audit, including no-call events and conflict status.
for obj,kind,old,new in [(p,'replacement','export_sha256','phase0_sha256'),(u,'pseudo_addition',None,'protein_sha256')]:
    for r in obj.itertuples():
        q=getattr(r,new);o=getattr(r,old) if old else ''
        x=primary.get(o,F);y=primary.get(q,F)
        event_rows.append(dict(acc=r.acc,kind=kind,locus=r.locus,contig=r.contig,start=r.start,end=r.end,strand=r.strand,protein_id=getattr(r,'protein_id',''),archive_sha256=o,alternative_sha256=q,eligible=bool(r.replacement_eligible if old else r.addition_eligible),opposite_overlap=bool(getattr(r,'opposite_strand_overlap_ge50',False)),joint_prior_support=bool(r.joint_prior_support),strict_similarity=bool(getattr(r,'stricter_similarity_exact',False)),refseq_intersection=bool(getattr(r,'refseq_only_exact',False)),archive_families=';'.join(sorted(x)),alternative_families=';'.join(sorted(y)),archive_ambiguous=o in ambig,alternative_ambiguous=q in ambig,archive_any_strict_families=';'.join(sorted(allhits.get(o,F))),alternative_any_strict_families=';'.join(sorted(allhits.get(q,F))),gained_families=';'.join(sorted(y-x)),lost_families=';'.join(sorted(x-y))))
ev=pd.DataFrame(event_rows)
ev.to_csv(R/'scenario_locus_events.csv.gz',index=False)
# Baseline family mapping, one row per original exported protein ID.
bcopy=bd.copy()
bcopy['nonconflicting_families']=bd.protein_sha256.map(lambda h:';'.join(sorted(primary.get(h,F))))
bcopy['any_strict_families']=bd.protein_sha256.map(lambda h:';'.join(sorted(allhits.get(h,F))))
bcopy['ambiguous_profile']=bd.protein_sha256.isin(ambig)
bcopy.to_csv(R/'archive_protein_family_calls.csv.gz',index=False)
# Reconstruct using additive family occurrence counts and replacement deltas.
for rule,calls in [('nonconflicting',primary),('any_strict',allhits)]:
    for name,(pm,um) in scenarios.items():
        psel=p[pm];usel=u[um]
        for acc,b in bd.groupby('acc',sort=True):
            pp=psel[psel.acc==acc];uu=usel[usel.acc==acc]
            b0={r.protein_id:calls.get(r.protein_sha256,F) for r in b.itertuples()}
            bsc=int(tf(b.scorable).sum());n0=sum(bool(s) for s in b0.values())
            fam0=Counter(f for s in b0.values() for f in s)
            class0=Counter(c for s in b0.values() for c in {family_class(f) for f in s})
            fnew=fam0.copy();cnew=class0.copy();pg=pl=pa=pc=0;fg=fl=0
            replaced_ids=set()
            for r in pp.itertuples():
                assert r.protein_id not in replaced_ids and r.protein_id in b0
                replaced_ids.add(r.protein_id)
                x=b0[r.protein_id];y=calls.get(r.phase0_sha256,F)
                pg+=not x and bool(y);pl+=bool(x) and not y
                pc+=bool(x) and bool(y) and x!=y
                fnew.subtract(x);fnew.update(y)
                fg+=len(y-x);fl+=len(x-y)
                cnew.subtract({family_class(f) for f in x});cnew.update({family_class(f) for f in y})
            for r in uu.itertuples():
                y=calls.get(r.protein_sha256,F)
                pa+=bool(y);fnew.update(y);fg+=len(y)
                cnew.update({family_class(f) for f in y})
            n1=n0+pg-pl+pa
            assert min(fnew.values(),default=0)>=0 and min(cnew.values(),default=0)>=0
            sc1=bsc+len(uu)
            basefam=set(fam0);newfam={f for f,v in fnew.items() if v>0}
            row=dict(acc=acc,rule=rule,scenario=name,baseline_total_records=len(b),baseline_scorable_records=bsc,replacements=len(pp),pseudo_additions=len(uu),updated_scorable_records=sc1,baseline_positive_loci=n0,updated_positive_loci=n1,paired_gained_positive_loci=pg,paired_lost_positive_loci=pl,paired_positive_family_changed=pc,pseudo_gained_positive_loci=pa,net_positive_loci=n1-n0,percent_change=pct(n1-n0,n0),baseline_per_1000=1000*n0/bsc,updated_per_1000=1000*n1/sc1,net_per_1000=1000*n1/sc1-1000*n0/bsc,baseline_family_richness=len(basefam),updated_family_richness=len(newfam),family_richness_change=len(newfam)-len(basefam),new_families_per_MAG=len(newfam-basefam),lost_families_per_MAG=len(basefam-newfam),baseline_locus_family_occurrences=sum(fam0.values()),updated_locus_family_occurrences=sum(fnew.values()),gained_locus_family_occurrences=fg,lost_locus_family_occurrences=fl)
            for c in ['GH','CE','PL','AA']:
                row['baseline_'+c]=class0[c];row['updated_'+c]=cnew[c]
            assert row['updated_locus_family_occurrences']-row['baseline_locus_family_occurrences']==fg-fl
            rows.append(row)
            for f in sorted(basefam|newfam):
                family_rows.append(dict(acc=acc,rule=rule,scenario=name,family=f,baseline=fam0[f],updated=fnew[f],net=fnew[f]-fam0[f],presence_gain=f not in basefam,presence_loss=f not in newfam))
df=pd.DataFrame(rows)
assert len(df)==96*len(scenarios)*2
df=df.merge(meta[['acc','isolate','Phylum','Completeness','Contamination','genome_gc','genome_nt','numerical_90_5','numerical_70_5']],on='acc',validate='many_to_one')
df.to_csv(R/'MAG_repertoire_comparison.csv',index=False)
fa=pd.DataFrame(family_rows)
fa.to_csv(R/'MAG_family_comparison.csv.gz',index=False)
sf=fa.groupby(['rule','scenario','family']).agg(baseline_locus_family_count=('baseline','sum'),updated_locus_family_count=('updated','sum'),net_occurrences=('net','sum'),baseline_carrier_MAGs=('baseline',lambda x:int((x>0).sum())),updated_carrier_MAGs=('updated',lambda x:int((x>0).sum())),new_carrier_MAGs=('presence_gain','sum'),lost_carrier_MAGs=('presence_loss','sum')).reset_index()
sf.to_csv(R/'pooled_family_comparison.csv',index=False)
# Per-MAG bootstrap, same index matrix for every prespecified scenario comparison.
rng=np.random.default_rng(10102026);ix=rng.integers(0,96,size=(20000,96))
def ci(v):
    v=np.asarray(v,dtype=float);v=v[np.isfinite(v)]
    return (float(np.percentile(v,2.5)),float(np.percentile(v,97.5))) if len(v) else (None,None)
def med(v):
    z=np.asarray(v,dtype=float);z=z[np.isfinite(z)]
    return float(np.median(z)) if len(z) else None
summ=[]
for (rule,scenario),v in df.groupby(['rule','scenario'],sort=False):
    v=v.sort_values('acc')
    a=v.baseline_positive_loci.to_numpy();b=v.updated_positive_loci.to_numpy()
    ap=v.baseline_scorable_records.to_numpy();bp=v.updated_scorable_records.to_numpy()
    delta=b-a;pctmag=v.percent_change.to_numpy();rate=v.net_per_1000.to_numpy()
    av=a[ix].sum(1);bv=b[ix].sum(1)
    boots=np.divide(100*(bv-av),av,out=np.full(len(av),np.nan),where=av>0)
    boot_med=np.median(delta[ix],axis=1)
    boot_density=1000*bv/bp[ix].sum(1)-1000*av/ap[ix].sum(1)
    finite=pctmag[np.isfinite(pctmag)]
    s=dict(rule=rule,scenario=scenario,MAGs=len(v),baseline_total=int(a.sum()),updated_total=int(b.sum()),net_total=int(delta.sum()),pooled_pct=pct(delta.sum(),a.sum()),pooled_pct_ci_low=ci(boots)[0],pooled_pct_ci_high=ci(boots)[1],median_MAG_net=float(np.median(delta)),median_MAG_net_ci_low=ci(boot_med)[0],median_MAG_net_ci_high=ci(boot_med)[1],median_MAG_pct=med(finite),pct_Q1=float(np.percentile(finite,25)) if len(finite) else None,pct_Q3=float(np.percentile(finite,75)) if len(finite) else None,pct_min=float(np.min(finite)) if len(finite) else None,pct_max=float(np.max(finite)) if len(finite) else None,zero_baseline=int((a==0).sum()),MAG_increase=int((delta>0).sum()),MAG_decrease=int((delta<0).sum()),MAG_same=int((delta==0).sum()),baseline_scorable=int(ap.sum()),updated_scorable=int(bp.sum()),baseline_positive_per_1000=1000*a.sum()/ap.sum(),updated_positive_per_1000=1000*b.sum()/bp.sum(),pooled_density_change=1000*b.sum()/bp.sum()-1000*a.sum()/ap.sum(),density_change_ci_low=ci(boot_density)[0],density_change_ci_high=ci(boot_density)[1],median_MAG_density_change=float(np.median(rate)),MAG_density_increase=int((rate>0).sum()),MAG_density_decrease=int((rate<0).sum()),MAG_density_same=int((rate==0).sum()),replacements=int(v.replacements.sum()),pseudo_additions=int(v.pseudo_additions.sum()),pair_gains=int(v.paired_gained_positive_loci.sum()),pair_losses=int(v.paired_lost_positive_loci.sum()),pair_positive_family_changed=int(v.paired_positive_family_changed.sum()),pseudo_gains=int(v.pseudo_gained_positive_loci.sum()),baseline_MAG_family_richness_median=med(v.baseline_family_richness),updated_MAG_family_richness_median=med(v.updated_family_richness),median_richness_change=med(v.family_richness_change),MAGs_richness_increase=int((v.family_richness_change>0).sum()),MAGs_richness_decrease=int((v.family_richness_change<0).sum()),baseline_family_occurrences=int(v.baseline_locus_family_occurrences.sum()),updated_family_occurrences=int(v.updated_locus_family_occurrences.sum()),gain_family_occurrences=int(v.gained_locus_family_occurrences.sum()),loss_family_occurrences=int(v.lost_locus_family_occurrences.sum()))
    f=sf[(sf.rule==rule)&(sf.scenario==scenario)]
    s.update(baseline_distinct_families=int((f.baseline_locus_family_count>0).sum()),updated_distinct_families=int((f.updated_locus_family_count>0).sum()),families_new_to_pool=int(((f.baseline_locus_family_count==0)&(f.updated_locus_family_count>0)).sum()),families_lost_from_pool=int(((f.baseline_locus_family_count>0)&(f.updated_locus_family_count==0)).sum()))
    summ.append(s)
s=pd.DataFrame(summ);s.to_csv(R/'repertoire_scenario_summary.csv',index=False)
print(s[['rule','scenario','baseline_total','updated_total','net_total','pooled_pct','median_MAG_pct','MAG_increase','MAG_decrease','MAG_same','pair_gains','pair_losses','pseudo_gains','baseline_positive_per_1000','updated_positive_per_1000','baseline_distinct_families','updated_distinct_families']].to_string(index=False))
# Descriptive strata only; sparse phyla shown as counts, not formal hypotheses.
strata=[]
for (rule,scenario),v in df.groupby(['rule','scenario']):
    for field in ['Phylum','numerical_90_5','numerical_70_5']:
        for group,z in v.groupby(field,dropna=False):
            strata.append(dict(rule=rule,scenario=scenario,stratum=field,group=group,MAGs=len(z),baseline=int(z.baseline_positive_loci.sum()),updated=int(z.updated_positive_loci.sum()),net=int(z.net_positive_loci.sum()),pooled_pct=pct(z.net_positive_loci.sum(),z.baseline_positive_loci.sum()),median_delta=med(z.net_positive_loci),increase=int((z.net_positive_loci>0).sum()),decrease=int((z.net_positive_loci<0).sum())))
pd.DataFrame(strata).to_csv(R/'taxonomic_quality_impact.csv',index=False)
# Count focal prior evidence set retained at common Z; strict evidence from prior B6 not invented.
hp=pd.read_csv(R/'inputs/matched_multilayer_highest_confidence.csv',keep_default_na=False)
hu=pd.read_csv(R/'inputs/pseudo_multilayer_highest_confidence.csv',keep_default_na=False)
prior=[]
for r in hp.itertuples():
    k=p[(p.acc==r.acc)&(p.locus==r.locus_v15)&(p.phase0_sha256==r.phase0_sha256_v15)&(p.export_sha256==r.export_sha256_v15)]
    assert len(k)==1
    z=k.iloc[0];new=primary.get(r.phase0_sha256_v15,F);old=primary.get(r.export_sha256_v15,F)
    expected={x for x in str(r.matching_CAZy_family).split(';') if x}
    prior.append(dict(cohort='paired',acc=r.acc,locus=r.locus_v15,alternative_sha256=r.phase0_sha256_v15,eligible=z.replacement_eligible,expected_prior_family=r.matching_CAZy_family,common_Z_families=';'.join(sorted(new)),prior_family_retained=bool(expected&new),archive_profile_positive=bool(old)))
for r in hu.itertuples():
    k=u[(u.coordinate_id==r.locus_id)&(u.protein_sha256==r.protein_sha256)];assert len(k)==1
    z=k.iloc[0];new=primary.get(r.protein_sha256,F)
    expected={x for x in str(r.matching_CAZy_family).split(';') if x}
    prior.append(dict(cohort='pseudo',acc=r.acc,locus=r.locus,alternative_sha256=r.protein_sha256,eligible=z.addition_eligible,expected_prior_family=r.matching_CAZy_family,common_Z_families=';'.join(sorted(new)),prior_family_retained=bool(expected&new),archive_profile_positive=False))
pd.DataFrame(prior).to_csv(R/'prior_joint_support_common_Z_recheck.csv',index=False)
print(pd.DataFrame(prior).groupby('cohort')[['eligible','prior_family_retained','archive_profile_positive']].sum())
print('Completed all repertoire and identity assertions.')
