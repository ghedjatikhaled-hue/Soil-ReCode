"""Independent endpoint verification; rebuild each repertoire as a dictionary of locus-family sets.
Requires pandas and numpy. Run after the preparation/scan and summarization scripts.
"""
from pathlib import Path
import pandas as pd, gzip, hashlib, json, collections, math
from itertools import combinations
R=Path(__file__).resolve().parent
def read(n):return pd.read_csv(R/n,keep_default_na=False)
def ck(label,x,y):
    if x!=y:raise AssertionError((label,x,y))
    print('PASS',label,x,flush=True)
def fam(s):return frozenset(s.split(';')) if s else frozenset()
# Re-evaluate domain conflicts directly from integer overlap.
hits=read('pooled_V15_strict_domain_hits.csv.gz')
receipt=json.loads((R/'joint_scan_receipt.json').read_text())
ck('strict domain rows',len(hits),receipt['reported_strict_domains'])
assert (hits.full_E<=1e-15).all() and (hits.domain_iE<=1e-15).all() and (hits.profile_coverage>=.70).all()
anycalls={};nonconf={}
for h,x in hits.groupby('protein_sha256',sort=False):
    a=x[['family','target_from','target_to']].to_records(index=False)
    if any(i.family!=j.family and 2*max(0,min(i.target_to,j.target_to)-max(i.target_from,j.target_from)+1)>=min(i.target_to-i.target_from+1,j.target_to-j.target_from+1) for i,j in combinations(a,2)):
        anycalls[h]=frozenset(x.family)
    else:
        anycalls[h]=nonconf[h]=frozenset(x.family)
ck('ambiguous sequence IDs',len(anycalls)-len(nonconf),len(read('conflicting_domain_profiles.csv')))
# Independent checksum verification of scan FASTA, including hash names.
unique=set();buf=[];name=None
with gzip.open(R/'pooled_unique_proteins.faa.gz','rt') as f:
    for line in f:
        if line.startswith('>'):
            if name is not None:assert hashlib.sha256(''.join(buf).encode()).hexdigest()==name and name not in unique;unique.add(name)
            name=line[1:].strip();buf=[]
        else:buf.append(line.strip())
    if name is not None:assert hashlib.sha256(''.join(buf).encode()).hexdigest()==name and name not in unique;unique.add(name)
ck('unique hashed input sequences',len(unique),receipt['Z'])
assert set(anycalls)<=unique
B=read('archive_protein_inventory.csv.gz');E=read('scenario_locus_events.csv.gz');M=read('MAG_repertoire_comparison.csv')
ck('archived MAGs',B.acc.nunique(),96)
ck('archived exported protein records',len(B),170520)
assert all(B.scorable);assert set(B.protein_sha256)<=unique
ck('unique baseline accession/protein IDs',len(B[['acc','protein_id']].drop_duplicates()),len(B))
P=E[E.kind=='replacement'];U=E[E.kind=='pseudo_addition']
ck('paired events',len(P),16126);ck('pseudo events',len(U),143356)
ck('joint paired selected',int(P.joint_prior_support.sum()),34)
ck('joint pseudo selected',int(U.joint_prior_support.sum()),516)
assert P.eligible.all() and U.eligible.all()
assert set(P.alternative_sha256)<=unique and set(U.alternative_sha256)<=unique
assert len(P[['acc','protein_id']].drop_duplicates())==len(P)
assert len(U[['acc','contig','start','end','strand']].drop_duplicates())==len(U)
assert not set(map(tuple,P[['acc','contig','start','end','strand']].to_numpy())).intersection(map(tuple,U[['acc','contig','start','end','strand']].to_numpy()))
# Directly reconstruct each updated proteome rather than compute changes by delta.
scenario={
'S1_joint_support':(P.eligible&P.joint_prior_support,U.eligible&U.joint_prior_support),
'S2_exact_homology_reconstruction':(P.eligible,U.eligible),
'S3_strict_paired_joint_pseudo':(P.eligible&P.strict_similarity,U.eligible&U.joint_prior_support),
'S2_exclude_opposite_overlap':(P.eligible,U.eligible&~U.opposite_overlap),
'S2_refseq_intersection':(P.eligible&P.refseq_intersection,U.eligible),
'S1_exclude_opposite_overlap':(P.eligible&P.joint_prior_support,U.eligible&U.joint_prior_support&~U.opposite_overlap)}
maps={'nonconflicting':nonconf,'any_strict':anycalls}
for rule,calls in maps.items():
    for name,(pm,um) in scenario.items():
        table=M[(M.rule==rule)&(M.scenario==name)].set_index('acc')
        for acc,z in B.groupby('acc'):
            a={r.protein_id:calls.get(r.protein_sha256,frozenset()) for r in z.itertuples()}
            v=a.copy()
            for r in P[pm & P.acc.eq(acc)].itertuples():v[r.protein_id]=calls.get(r.alternative_sha256,frozenset())
            for r in U[um & U.acc.eq(acc)].itertuples():
                k=f'pseudo|{r.contig}|{r.start}|{r.end}|{r.strand}'
                assert k not in v;v[k]=calls.get(r.alternative_sha256,frozenset())
            row=table.loc[acc]
            assert sum(map(bool,a.values()))==row.baseline_positive_loci and sum(map(bool,v.values()))==row.updated_positive_loci
            assert len(set.union(set(),*map(set,a.values())))==row.baseline_family_richness
            assert len(set.union(set(),*map(set,v.values())))==row.updated_family_richness
            assert len(v)==row.updated_scorable_records
            assert sum(map(len,a.values()))==row.baseline_locus_family_occurrences and sum(map(len,v.values()))==row.updated_locus_family_occurrences
            assert abs(1000*sum(map(bool,v.values()))/len(v)-row.updated_per_1000)<1e-8
        print('PASS direct reconstruction',rule,name,'MAGs',len(table),flush=True)
s=read('repertoire_scenario_summary.csv')
for r in s.itertuples():
    t=M[(M.rule==r.rule)&(M.scenario==r.scenario)]
    assert t.baseline_positive_loci.sum()==r.baseline_total and t.updated_positive_loci.sum()==r.updated_total
    assert t.paired_gained_positive_loci.sum()-t.paired_lost_positive_loci.sum()+t.pseudo_gained_positive_loci.sum()==r.net_total
    assert r.net_total==r.updated_total-r.baseline_total
    assert r.MAG_increase+r.MAG_decrease+r.MAG_same==96
    assert math.isclose(r.pooled_pct,100*r.net_total/r.baseline_total,abs_tol=1e-10)
print('ALL REPERTOIRE VERIFICATION CHECKS PASSED.',flush=True)
