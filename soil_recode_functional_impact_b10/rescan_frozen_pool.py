"""Repeat the joint scan from the provided frozen query pool; requires exact model file."""
from pathlib import Path
import sys,gzip,hashlib,pyhmmer,csv,time,re,json
R=Path(__file__).resolve().parent
modelpath=Path(sys.argv[1]); out=Path(sys.argv[2]); out.mkdir(parents=True,exist_ok=True)
assert out.resolve()!=R.resolve(), 'Use separate output directory to preserve frozen results'
A=pyhmmer.easel.Alphabet.amino();block=pyhmmer.easel.DigitalSequenceBlock(A)
with gzip.open(R/'pooled_unique_proteins.faa.gz','rt') as f:
    while True:
        h=f.readline().strip()
        if not h:break
        aa=f.readline().strip();h=h[1:]
        assert hashlib.sha256(aa.encode()).hexdigest()==h
        block.append(pyhmmer.easel.TextSequence(name=h.encode(),sequence=aa).digitize(A))
Z=len(block);assert Z==328510
with modelpath.open('rb') as f:hmms_hash=hashlib.file_digest(f,'sha256').hexdigest()
with pyhmmer.plan7.HMMFile(str(modelpath)) as f:models=list(f)
assert len(models)==626
assert hmms_hash==json.loads((R/'joint_scan_receipt.json').read_text())['hmm_sha256'], 'Model library checksum differs; do not compare as identical scan' 
def dec(x):return x.decode() if isinstance(x,bytes) else str(x)
def fam(x):return re.match(r'^(GH|CE|PL|AA)\d+',dec(x)).group()
models.sort(key=lambda h: h.name)
t=time.monotonic();n=0
with gzip.open(out/'pooled_V15_strict_domain_hits.csv.gz','wt',compresslevel=4) as f:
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
(out/'joint_scan_receipt.json').write_text(json.dumps(receipt,indent=2));print(receipt,flush=True)
