"""Fixed-Z joint HMM scan of archived proteins and prior evidence-supported alternatives.
Run from any directory with workspace layout B3/B4/B6/B7 alongside B10.
"""
from pathlib import Path
import gzip,csv,hashlib,re,json,time,bisect,collections,sys
from urllib.parse import unquote
import pandas as pd
import pyhmmer
from itertools import combinations
R=Path(__file__).resolve().parent; WS=R.parent
B3=WS/'soil_recode_reannotation_b3'; B4=WS/'soil_recode_external_b4'; B6=WS/'soil_recode_validation_b6'
def fasta(p):
    opener=gzip.open if p.suffix=='.gz' else open
    with opener(p,'rt') as f:
        key=None;seq=[]
        for l in f:
            if l.startswith('>'):
                if key is not None:yield key,''.join(seq).upper().rstrip('*')
                key=l[1:].split()[0];seq=[]
            else:seq.append(l.strip())
        if key is not None:yield key,''.join(seq).upper().rstrip('*')
def sha(a):return hashlib.sha256(a.encode()).hexdigest()
def truth(x):return str(x).lower()=='true'
def key(r):return (r.acc,r.contig,int(r.start),int(r.end),r.strand)
def coord_id(r):return '|'.join(map(str,key(r)))
valid_chars=set('ACDEFGHIKLMNPQRSTVWYBXZJUO')
seqs={}; baseline=[]; archives={}; gff_rows=[]; coverage=[]
def add(aa):
    if not aa or set(aa)-valid_chars:return ''
    h=sha(aa);seqs.setdefault(h,aa);return h
ps=sorted((B4/'original_proteins').glob('*.faa.gz'));assert len(ps)==96
# Verify raw FASTA bytes match the previous retrieval receipt, not a freshly changed archive.
receipts=json.loads((B4/'original_protein_receipts.json').read_text())
expected={r['acc']:r['sha256'] for batch in receipts for r in batch['retained']}
assert len(expected)==96
for p in ps:
    acc=p.name.removesuffix('.faa.gz')
    with gzip.open(p,'rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==expected[acc],acc
    byid={};dups=0
    for pid,aa in fasta(p):
        h=add(aa)
        if pid in byid:
            dups+=1
            assert byid[pid]['protein_sha256']==h and byid[pid]['aa_length']==len(aa),(acc,pid,'ID conflict')
            continue
        byid[pid]=dict(acc=acc,protein_id=pid,protein_sha256=h,aa_length=len(aa),scorable=bool(h))
    archives[acc]=byid
    b=collections.defaultdict(list)
    gf=B3/'negev_gff'/f'{acc}.gff'
    for l in gf.open():
        if l.startswith('##FASTA'):break
        x=l.rstrip('\n').split('\t')
        if len(x)!=9 or x[2]!='CDS':continue
        a={k:unquote(v) for k,v in (a.split('=',1) for a in x[8].split(';') if '=' in a)}
        pid=a.get('protein_id','')
        if pid not in byid:continue
        c=dict(acc=acc,protein_id=pid,contig=x[0],start=int(x[3]),end=int(x[4]),strand=x[6],locus=a.get('locus_tag',''),phase=x[7])
        b[pid].append(c);gff_rows.append(c)
    for pid,v in byid.items():
        matches=b[pid];v['gff_CDS_rows']=len(matches);v['locus']=matches[0]['locus'] if len(matches)==1 else '';baseline.append(v)
    coverage.append(dict(acc=acc,archive_unique_ids=len(byid),duplicate_ID_records=dups,scorable=sum(v['scorable'] for v in byid.values()),has_GFF_CDS=sum(bool(b[p]) for p in byid),unique_GFF_CDS=sum(len(b[p])==1 for p in byid)))
bd=pd.DataFrame(baseline);gd=pd.DataFrame(gff_rows)
bd.to_csv(R/'archive_protein_inventory.csv.gz',index=False)
gd.to_csv(R/'archive_protein_CDS_crosswalk.csv.gz',index=False)
pd.DataFrame(coverage).to_csv(R/'archive_input_coverage.csv',index=False)
print('Baseline records',len(bd),'scorable',int(bd.scorable.sum()),'unique sequences',len(seqs),'GFF mapped',int((bd.gff_CDS_rows>0).sum()),'multisegment',(bd.gff_CDS_rows>1).sum(),flush=True)
# Match prior independent paired evidence by full coordinate and protein ID, then verify actual exported hash.
k=['acc','contig','start','end','strand','locus','protein_id']
pairs=pd.read_csv(B6/'paired_all_32383_Pyrodigal_validation.csv.gz',keep_default_na=False)
full=pd.read_csv(B6/'all_32383_external_paired_evidence.csv.gz',usecols=k+['phase0_sha256','export_sha256'],keep_default_na=False)
assert len(pairs)==len(full)==32383
pairs=pairs.merge(full,on=k,validate='one_to_one')
pairs=pairs[(pairs.external_state=='phase0_only') & pairs.exact_phase0_pyrodigal].copy()
assert len(pairs)==16126
high=pd.read_csv(B6/'matched_multilayer_highest_confidence.csv')
assert len(high)==34
highkeys=set(zip(high.acc,high.locus_v15,high.phase0_sha256_v15,high.export_sha256_v15))
pairs['joint_prior_support']=[(r.acc,r.locus,r.phase0_sha256,r.export_sha256) in highkeys for r in pairs.itertuples()]
assert int(pairs.joint_prior_support.sum())==34
pairs['refseq_only_exact']=pairs.RefSeq_only_state.eq('phase0_only')
pairs['stricter_similarity_exact']=pairs.external_high_identity_state.eq('phase0_only')
assert (int(pairs.refseq_only_exact.sum()),int(pairs.stricter_similarity_exact.sum()))==(14233,8323)
pidcounts=pairs.groupby(['acc','protein_id']).size()
gff_by_pid={(a,p):x.to_dict('records') for (a,p),x in gd.groupby(['acc','protein_id'],sort=False)}
eligible=[];reasons=[]
for r in pairs.itertuples():
    entry=archives[r.acc].get(r.protein_id)
    g=gff_by_pid.get((r.acc,r.protein_id),[])
    reason=''
    if pidcounts.loc[(r.acc,r.protein_id)]!=1:reason='duplicate_paired_ID'
    elif entry is None or not entry['scorable']:reason='archive_ID_missing_or_unscorable'
    elif entry['protein_sha256']!=r.export_sha256:reason='archive_hash_not_matched'
    elif len(g)!=1 or (g[0]['contig'],g[0]['start'],g[0]['end'],g[0]['strand'],g[0]['locus'])!=(r.contig,r.start,r.end,r.strand,r.locus):reason='CDS_not_exact_unique'
    eligible.append(not reason);reasons.append(reason)
pairs['replacement_eligible']=eligible;pairs['exclusion_reason']=reasons
need=set(pairs.phase0_sha256);found=set()
for h,aa in fasta(B6/'all_query_sequences.faa'):
    if h in need:
        assert sha(aa)==h and add(aa)==h;found.add(h)
assert found==need
pairs.to_csv(R/'paired_replacement_mapping.csv.gz',index=False)
print('Pairs',len(pairs),'eligible',sum(eligible),'joint',int(pairs.joint_prior_support.sum()),'strict',int(pairs.stricter_similarity_exact.sum()),'excluded',collections.Counter(reasons),flush=True)
# Prior exact recovery pseudo/no-ID: audit collisions with protein-linked archived CDS.
pseudo=pd.read_csv(B4/'projectwide_rescued_protein_mapping.csv.gz',keep_default_na=False)
assert len(pseudo)==143356
pseudo['coordinate_id']=[coord_id(r) for r in pseudo.itertuples()]
assert pseudo.coordinate_id.nunique()==len(pseudo)
assert not (set(pseudo.coordinate_id)&set(coord_id(r) for r in pairs.itertuples()))
hps=pd.read_csv(B6/'pseudo_multilayer_highest_confidence.csv',keep_default_na=False)
assert len(set(hps.locus_id))==516
hk=set(zip(hps.locus_id,hps.protein_sha256))
pseudo['joint_prior_support']=[(r.coordinate_id,r.protein_sha256) in hk for r in pseudo.itertuples()]
assert int(pseudo.joint_prior_support.sum())==516
locus_tags=set(zip(gd.acc,gd.locus))-{(a,'') for a in archives}
idx={}
for (a,c),f in gd.groupby(['acc','contig'],sort=False):
    z=sorted((x.start,x.end,x.strand,x.protein_id) for x in f.itertuples())
    starts=[x[0] for x in z];maxend=[];m=0
    for x in z:m=max(m,x[1]);maxend.append(m)
    idx[a,c]=(z,starts,maxend)
out=[]
for r in pseudo.itertuples():
    same=other=False; exact=False; max_same=max_other=0.;clash=[]
    z,starts,maxend=idx.get((r.acc,r.contig),([],[],[]))
    i=bisect.bisect_right(starts,r.end)-1
    while i>=0 and maxend[i]>=r.start:
        lo,hi,strand,pid=z[i];i-=1
        ov=max(0,min(hi,r.end)-max(lo,r.start)+1)
        frac=ov/min(r.end-r.start+1,hi-lo+1)
        if ov:
            if strand==r.strand:
                max_same=max(max_same,frac)
                if lo==r.start and hi==r.end:exact=True
                if frac>=.5:same=True;clash.append(pid)
            else:
                max_other=max(max_other,frac)
                if frac>=.5:other=True
    tag=bool(r.locus and (r.acc,r.locus) in locus_tags)
    out.append((tag,same,other,exact,max_same,max_other,';'.join(sorted(set(clash))),not(tag or same or exact)))
for i,c in enumerate(('locus_tag_collision','same_strand_overlap_ge50','opposite_strand_overlap_ge50','exact_archive_CDS','max_same_overlap_shorter','max_opposite_overlap_shorter','same_strand_clashing_ids','addition_eligible')):
    pseudo[c]=[x[i] for x in out]
assert len(pseudo.coordinate_id)==pseudo.coordinate_id.nunique()
need=set(pseudo.protein_sha256);found=set()
for h,aa in fasta(B4/'projectwide_rescued_unique_proteins.faa.gz'):
    assert h in need and sha(aa)==h and add(aa)==h;found.add(h)
assert found==need
pseudo.to_csv(R/'pseudo_addition_mapping.csv.gz',index=False)
print('Pseudo',len(pseudo),'eligible',int(pseudo.addition_eligible.sum()),'joint eligible',int((pseudo.addition_eligible&pseudo.joint_prior_support).sum()),'tag collisions',sum(pseudo.locus_tag_collision),'same overlap',sum(pseudo.same_strand_overlap_ge50),'opposite overlap',sum(pseudo.opposite_strand_overlap_ge50),flush=True)
# Entire pooled sequence database, one search, fixed Z.
pool=R/'pooled_unique_proteins.faa.gz'
A=pyhmmer.easel.Alphabet.amino();block=pyhmmer.easel.DigitalSequenceBlock(A)
with gzip.open(pool,'wt',compresslevel=4) as f:
    for h,aa in sorted(seqs.items()):
        f.write(f'>{h}\n{aa}\n')
        block.append(pyhmmer.easel.TextSequence(name=h.encode(),sequence=aa).digitize(A))
Z=len(block);print('Joint pool unique proteins',Z,flush=True)
del seqs,baseline,gff_rows,archives,coverage,bd,gd,gff_by_pid,idx,pairs,pseudo,found,need
modelpath=B3/'dbCAN_V15_GH_CE_PL_AA.hmm'
with modelpath.open('rb') as f:hmms_hash=hashlib.file_digest(f,'sha256').hexdigest()
with pyhmmer.plan7.HMMFile(str(modelpath)) as f:models=list(f)
assert len(models)==626
def dec(x):return x.decode() if isinstance(x,bytes) else str(x)
def fam(x):return re.match(r'^(GH|CE|PL|AA)\d+',dec(x)).group()
models.sort(key=lambda h: h.name)
t=time.monotonic();n=0
with gzip.open(R/'pooled_V15_strict_domain_hits.csv.gz','wt',compresslevel=4) as f:
    w=csv.writer(f);w.writerow(['protein_sha256','model','family','full_E','domain_iE','domain_score','profile_coverage','target_from','target_to'])
    for i,hits in enumerate(pyhmmer.hmmer.hmmsearch(models,block,cpus=7,E=1e-10,domE=1e-10,Z=Z),1):
        for hit in hits:
            if not hit.reported:continue
            for d in hit.domains:
                if not d.reported:continue
                al=d.alignment;cov=(al.hmm_to-al.hmm_from+1)/hits.query.M
                if hit.evalue<=1e-15 and d.i_evalue<=1e-15 and cov>=.7:
                    w.writerow([dec(hit.name),dec(hits.query.name),fam(hits.query.name),hit.evalue,d.i_evalue,d.score,cov,al.target_from,al.target_to]);n+=1
        if i<=3 or i%50==0:
            print(f'HMM {i}/{len(models)}: hits={n}; elapsed={time.monotonic()-t:.1f}s',flush=True);f.flush()
receipt=dict(dbCAN_version='15',hmm_sha256=hmms_hash,models=len(models),Z=Z,full_E_max=1e-15,domain_iE_max=1e-15,profile_coverage_min=.7,reported_strict_domains=n,elapsed_seconds=time.monotonic()-t,pyhmmer_version=pyhmmer.__version__)
(R/'joint_scan_receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
